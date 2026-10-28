import React, {useContext, useState, useEffect, useMemo} from 'react';

import {makeStyles} from '@material-ui/core/styles';
import {WorkspaceContext} from '../../contexts/workspace_context';
import {outputUINames, outputUIsWithInputsReady, stepOfName} from '../../selectors/workflow_selectors';
import {useWorkspace} from '../../contexts/workspace_context';
import { VulcanConfig } from '../../api_types';
import StepIconName from './drawers/step_elements/step_icon_name';
import FlatButton from 'etna-js/components/flat-button'
import Grid from '@material-ui/core/Grid';
import Drawer from '@material-ui/core/Drawer';
import IconButton from '@material-ui/core/IconButton';
import List from '@material-ui/core/List';
import ListItem from '@material-ui/core/ListItem';
import Typography from '@material-ui/core/Typography';
import ChevronRightIcon from '@material-ui/icons/ChevronRight';
import ChevronLeftIcon from '@material-ui/icons/ChevronLeft';

const useStyles = makeStyles((theme) => ({
  steps: {
    borderLeft: '1px solid #ccc'
  },
  stepsOpen: {
    width: '500px'
  },
  stepsClosed: {
    width: '60px'
  },
  step: {
    width: '100%',
    border: '1px solid red',
    height: '30px',
    display: 'flex',
    padding: '5px 10px',
    background: '#f2eeee',
    alignItems: 'center',
    borderRadius: '2px',
    position: 'relative',
    boxShadow: '0 0 5px #ccc'
  },
  inputbox: {
    position: 'absolute',
    display: 'flex',
    right: 5,
    top: -5,
    width: '100%',
    justifyContent: 'flex-end'
  },
  outputbox: {
    position: 'absolute',
    display: 'flex',
    right: 5,
    bottom: 5,
    width: '100%',
    justifyContent: 'flex-end'
  },
  input: {
    width: '10px',
    height: '10px',
    border: '1px solid black',
    background: 'orange',
    borderRadius: '50%',
  },
  output: {
    position: 'absolute',
    width: '10px',
    height: '10px',
    border: '1px solid black',
    background: 'green',
    borderRadius: '50%',
  }
}));

const Step = ({name, files}) => {
  const classes = useStyles();

  return <div className={ classes.step }>
  {name}
  {
    files.inputs.length > 0 && <div className={ classes.inputbox}>
      {
        files.inputs.map(
          input => <div key={input} className={ classes.input } title={ input }/>
        )
      }
    </div>
  }
  {
    files.outputs.length > 0 && <div className={ classes.outputbox}>
      {
        files.outputs.map(
          output => <div key={output} className={ classes.output } title={ output }/>
        )
      }
    </div>
  }
  </div>
}

export default function StepsList() {
  const [open, setOpen] = useState(true);
  const {state: { workspaceDetails } } = useContext(WorkspaceContext);

  const classes = useStyles();

  function handleToggle() {
    setOpen(!open);
  }

  const stepFiles = useMemo(
    () => {
      if (!workspaceDetails.filegraph) return {};
      return Object.fromEntries(
        workspaceDetails.filegraph.map( r => [ r.rule, r ] )
      );
    }, [ workspaceDetails ]
  );

  console.log({stepFiles});

  if (!workspaceDetails || Object.keys(workspaceDetails).length == 0) return null;

  const stepNamesToStepIconNames = (step, index) => (
    <div key={index} className='step'>
      <StepIconName step={stepOfName(step, workspaceDetails.vulcan_config)}/>
    </div>
  )
  console.log({workspaceDetails});

  return (
    <Grid className={ `${classes.steps} ${open ? classes.stepsOpen : classes.stepsClosed}` } >
      <Grid 
        style={{ borderBottom: '1px solid red' }}
        alignItems='center' container>
        <IconButton onClick={ () => setOpen(!open) }>
          { open ? <ChevronRightIcon/> : <ChevronLeftIcon/> }
        </IconButton>
        { open && <Typography component="span">Progress</Typography> }
      </Grid>
      <List>
        {workspaceDetails.dag_flattened.map(
          stepName => <ListItem key={stepName}>
            <Step name={stepName} files={stepFiles[stepName]}/>
          </ListItem>
        )}
      </List>
    </Grid>
  );
};
